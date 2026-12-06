# Public program incidence and linear-basis specialization of ExtAlu

## Scope and source evidence

This independent experiment specializes the **same complete 84 explicit ExtAlu assertions**, 61-coefficient zerocheck skip message, subgroup claim, 100-column GKR linear form, and all original 100-column first-fold outputs. It extends the corrected source-order [joint skip experiment](joint-skip.md), not the older sign-reversed ExtAlu transcription. It runs standalone single-thread C with synthetic operand values and challenge inputs. No Rust AIR extraction, actual executor, lookup proof, transcript, subsequent binary rounds or complete proof was run; no proof system, statement, commitment, verifier, security parameter or cryptographic assumption is changed.

Pinned Ziren source `6dfbec033e36ebf8231a785fb509fd0f5451f609`:

- [ExtAlu chip and `four_ops` test](https://github.com/ProjectZKM/Ziren/blob/6dfbec033e36ebf8231a785fb509fd0f5451f609/crates/recursion/core/src/chips/alu_ext.rs): four entries per row, complete explicit assertion order, preprocessed flags/addresses/multiplicities, deterministic filtering of the program's ExtAlu instructions and zero padding. `is_div_active + is_div_soundness` is the actual division gate.
- [Instruction constructor](https://github.com/ProjectZKM/Ziren/blob/6dfbec033e36ebf8231a785fb509fd0f5451f609/crates/recursion/core/src/runtime/instruction.rs), [opcode](https://github.com/ProjectZKM/Ziren/blob/6dfbec033e36ebf8231a785fb509fd0f5451f609/crates/recursion/core/src/runtime/opcode.rs), [address / IO layout](https://github.com/ProjectZKM/Ziren/blob/6dfbec033e36ebf8231a785fb509fd0f5451f609/crates/recursion/core/src/lib.rs), [row rounding](https://github.com/ProjectZKM/Ziren/blob/6dfbec033e36ebf8231a785fb509fd0f5451f609/crates/core/machine/src/utils/mod.rs).
- [Recursion program](https://github.com/ProjectZKM/Ziren/blob/6dfbec033e36ebf8231a785fb509fd0f5451f609/crates/recursion/core/src/runtime/program.rs): `iter_instructions` flattens the analyzed sequence in deterministic execution order; `setup_digest` binds serialized instructions, total memory and shape. [Compiler](https://github.com/ProjectZKM/Ziren/blob/6dfbec033e36ebf8231a785fb509fd0f5451f609/crates/recursion/compiler/src/circuit/compiler.rs): lowers DSL extension ops, including division-based assertions, to ExtAlu instructions. [Program constructors](https://github.com/ProjectZKM/Ziren/blob/6dfbec033e36ebf8231a785fb509fd0f5451f609/crates/recursion/circuit/src/machine/programs.rs) build Normalize, GlobalRound, Compose, Deferred and Wrap from verifier bodies; the existing `measure_normalize_program_instruction_count` test builds a public dummy-witness-shaped Normalize program. [Program cache](https://github.com/ProjectZKM/Ziren/blob/6dfbec033e36ebf8231a785fb509fd0f5451f609/crates/prover/src/program_cache.rs) **already caches programs and setup digests**, with separate proving-key reuse. A proposed plan would be additional derived public data owned by such a program/key, not a claim to invent that cache. A stage name or unverified shape name is insufficient cache identity.
- [Univariate skip](https://github.com/ProjectZKM/Ziren/blob/6dfbec033e36ebf8231a785fb509fd0f5451f609/crates/pcs/src/shard_level/univariate_skip.rs): fixed 16-node interpolation, original challenge order, 61 coefficients. This experiment uses the prior stronger shared-FFT degree-aware path, not the upstream dense loop, as the comparison.

The `four_ops` public test creates 1,000 instruction groups. Group i initializes two extension values at addresses `6*i` and `6*i+1`, then emits AddE, SubE, MulE, DivE with multiplicity 1 and output addresses `6*i+2 .. 6*i+5`; memory operations are interleaved but excluded by the ExtAlu preprocessor. Each resulting ExtAlu row has the four fixed slots and the same two operand addresses in all slots. The two division flags are 1 and 0. The raw ExtAlu height is 1,000; unpinned row rounding pads to 1,024, i.e. 62 full blocks, one eight-row tail, and one fully zero block. Shape 0 at real=1000 reconstructs **this exact instruction/selector/address/multiplicity layout**, with independently generated valid operand values and challenge inputs. It is not a run of the upstream Rust test or its RNG. The logical C column order is documented in the included source and is not a Rust `repr(C)` claim. The other sizes and patterns are synthetic structural controls, not measured production distributions.

The current environment has a C compiler, but no Rust toolchain or working upstream dependency download. No Normalize/Compose/Wrap compiler output or production histogram was obtained. The actual public Normalize test is a useful next extraction boundary, but merely reading its build code cannot establish the distribution of its lowered instructions. No upstream or private repository changes are made here.

## 1. The public program defines a subspace of valid trace columns

For a 16-row ExtAlu block, write 12 vector-valued main columns (four slots times out/in1/in2), each with five base coefficients. Treat padding as a separate tag, not address 0. Build linear equations entirely from the preprocessed program:

1. Two vectors with identical 16-entry address-and-padding signatures have equal values at each row on a consistent memory trace.
2. An entirely unpopulated slot has zero main vectors.
3. For a slot containing only AddE instructions or zero padding, `out-in1-in2=0` on all 16 nodes. For only SubE or padding, `out-in1+in2=0`. Do not use such an equation for mixed add/sub, multiplication, division or arbitrary witness-dependent flags.

Let R be the matrix of these public linear equations over KoalaBear. Exact RREF constructs a section T with `R*T=0`, free original columns U and `X=T*U`. Pivot order removes columns not needed by the current skip groups first, then one-coset columns before two-coset columns. It is a deterministic basis, not an optimality proof. Every omitted actual coordinate is **explicitly compared** with its reconstructed value before the optimized message is generated; inconsistent data is rejected, not substituted. The public plan retains every preprocessed word and exact shape, rejects stale program input, and depends on no witness value or transcript challenge. It does not infer address equality across different padding patterns. The actual executor's memory and lookup rules remain mandatory; no claim is made that all arbitrary witness arrays or future AIRs satisfy these identities.

The same basis commutes with every linear evaluation in the skip and the first fold. If L is interpolation, evaluation, or restriction, then `L(X)=T*L(U)`. For the GKR linear term, `beta^T*X=(T^T*beta)^T*U`; each original Horner coefficient keeps its meaning. For nonlinear constraints, first reconstruct exactly the necessary original inputs and evaluate the unchanged constraints. A certified zero linear residual may be omitted even when its public gate is nonconstant due to padding; its underlying equation has been checked on every domain row. The original GKR column order, preprocessed columns, and all original folded outputs are preserved. This is a program-specific calculation graph, not a global change of AIR feature rank or proof format. Neither address equality nor linear elimination relaxes lookup proof obligations.

For a free vector whose address/padding signature repeats every m nodes, m in {1,2,4,8,16}, verify all repeated witness values. Its interpolant is `p(Z)=q(Z^(16/m))`, with `deg q < m`: on the original subgroup the expression has the required values, and uniqueness proves the identity. Evaluate with an m-point inverse FFT and a forward FFT at the correct powered coset; broadcast the result to the original 16 points. For m=1 it is constant. For a first-fold challenge r, aggregate the original 16 Lagrange weights by index modulo m, then use those m weights. This is not a reduction in number of committed rows or proof queries. The independent 160-case comparison checks all five periods against the full transform on both cosets.

For the full blocks of the public four_ops pattern, address equality alone gives six independent vectors (30 scalar main columns) instead of 12 (60). The uniform add/sub relations reduce six to four (20 scalar main columns): shared in1/in2 and the independent mul/div outputs. Two active nonlinear slots therefore need four vectors rather than six. The same map reconstructs the 12 original vectors for the first fold. The full public sample includes 63 nonempty blocks: direct basis count 768, address basis 378, linear basis 252. A fully padded block has zero basis in the two reduced plans. The calculation does not omit any of the 100 output columns.

## 2. Compared modes and cost boundaries

- SelectorWide and JointSelector call the unchanged corrected prior experiment (`joint-skip.c`, SHA-256 `820c0967af271dcd6064540de9110f76758ded829db246e20662aa65649de299`).
- PlanDirect caches only public gate classifications and FFT values, using the full original main basis. PlanControl calls identical code (A/A).
- PlanAlias uses the same plan, adds public address/padding equality and periodic signatures; it transposes the GKR linear form and reconstructs all original first-fold columns. If all 12 vectors remain independent the GKR path stays direct.
- PlanLinear additionally uses the checked uniform add/sub relations and sparse exact basis maps, with the same RLC, wide ring multiplication and fold semantics. Only the public plan persists. Beta powers, dual weights, skip challenge, equality weights, validation, transforms, residuals, allocation and all output recovery are charged per proof. No challenge-dependent or private data are cached across proofs.

All six modes emit the complete declared skip and first fold. PlanDirect is a stronger incremental baseline than the prior selector optimization. JointSelector remains a separate control; no combined-address-plus-joint candidate is admitted in this study. The proposed public gate pattern aggregation before high-order reconstruction was not executed here: public address incidence exposed a better directly testable opportunity, and the actual frequency of repeated *nonconstant* gate patterns in compiled programs is still unknown. No new 9/4 or geometric-compressor implementation is claimed. The previously rejected generic one-ring merge is not reopened.

Shapes: 0 = fixed slot Add/Sub/Mul/Div; 1 = rotated mixed four-op pattern with shared operands; 2 = rotated mixed but distinct operand addresses (negative control); 3 = fixed slots with public repeated operand-address periods 1/2/4/8; 4 = shared mixed operands, partial final slot and varying division gate (0/1/2), including padding. Heights real 1000,4093,16384; padded by the source rule to 1024,4096,16384. Only shape 0 real 1000 is the source test layout. Other shape/sizes are constructed inputs, not measured production distributions.

Single-thread GCC 14.2.0 x86-64, `-O3 -march=native`. Three independent serial processes with seeds 123,456,789 and five rotated samples per shape, mode and process. Warm (plan built before timer) and cold (fresh plan allocation/build/use/free inside timer) each have **1,350** timed samples. Output comparison and output-buffer free are outside all timers; fixtures, input challenges, roots and field-only tables are outside. Cold times include exact public address scanning, rank computation, public gate FFTs, allocation/free and guard. Warm times include the guard comparing every public preprocessed word and every omitted private coordinate, rather than trusting the plan blindly. Plan payload is 6,320 bytes/block (404,480 bytes at 1,024 rows, 6,471,680 at 16,384). This includes an intentionally uncompressed public trace copy, gate table and linear plan; it is a cost to qualify, not process RSS or a proposed final production storage layout. No hardware counters or ARM results.

Each execution runs 30 complete small fixtures, 150 alternate paths, 2,400 independent Lagrange/Horner point and subgroup-sum checks, all original folded cells against direct evaluation, 25 witness inconsistency rejections before output mutation, 30 independent-witness/changed-challenge reuse checks with byte-identical public plan and 30 stale public plan rejections, plus 160 independent two-coset period checks. The 30 reuse checks also compare all outputs to the direct computation. All timed outputs match the unchanged selector reference. The sanitizer build runs the same validation plus 30 small timed calls. Three separate COUNT processes yield 270 records with identical non-timing fields across seeds. Preliminary exploration used an earlier implementation; it is excluded from the reported series. COUNT is not timing evidence. `mul+add+2*wide-red` is the prior canonical logical field-operation convention; it does not count memory copies or comparisons as field operations. Public comparison and plan memory costs are included in native timings.

## 3. Results

Paired ratios are medians of the three per-process median ratios; marginal times are medians of per-process medians and their ratio need not equal the paired statistic. Warm same-source A/A range 0.88137..1.05258 across shapes/seeds; cold 0.95880..1.13660. These are not confidence intervals.

| Shape / real rows | PlanDirect ms warm | PlanAlias ms warm | PlanLinear ms warm | Alias/direct warm | Linear/direct warm | Linear/alias warm | Linear/direct cold |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0 / **1000 public test** | 1.544 | 1.393 | 1.335 | .8946 | .8568 | .9591 | .9512 |
| 0 / 4093 | 6.176 | 5.343 | 5.200 | .8680 | .8399 | .9708 | .9422 |
| 0 / 16384 | 25.282 | 21.833 | 21.088 | .8704 | .8409 | .9659 | .9317 |
| 1 / 16384 | 62.772 | 52.719 | 52.705 | .8339 | .8323 | .9997 | .8999 |
| 2 / 16384 | 63.376 | 63.777 | 63.367 | 1.0033 | 1.0020 | .9987 | 1.0313 |
| 3 / 16384 | 24.915 | 20.194 | 19.612 | .8085 | .7791 | .9712 | .8669 |
| 4 / 16384 | 63.325 | 52.809 | 52.207 | .8361 | .8284 | .9963 | .8785 |

For the source layout the warm per-seed PlanLinear/PlanDirect ratios range .83781..87460; the median reduction is 14.32%. The prior SelectorWide and JointSelector marginal times are 1.607 and 1.707 ms. Cold linear/direct ranges .92826..1.04068, median .95117, and cold linear/alias is 1.00051. The additional linear relations deliver a 4.10% warm median reduction versus address reuse alone, below a robust separate incremental admission claim. At 16,384 shared mixed rows, cold linear vs the strongest of existing SelectorWide, PlanDirect and JointSelector is .94522 (the cold PlanDirect alone is a weaker comparator); address-only remains a useful simpler candidate. For the distinct-address shape, warm gains disappear and cold loses to JointSelector (linear/strongest ratio 1.09757 at 16384). Do not globally enable these plans merely from arithmetic reductions. Shape selection can depend on public incidence only; the study does not execute such an adaptive production dispatcher.

| Shape / real rows | PlanDirect logical ops | PlanAlias logical ops | PlanLinear logical ops | Direct -> linear FFT count |
|---|---:|---:|---:|---:|
| 0 / 1000 | 2,854,390 | 2,123,170 | 1,927,320 | 3,895 -> 2,565 |
| 0 / 16384 | 44,408,264 | 32,908,744 | 29,785,544 | 61,465 -> 40,985 |
| 1 / 16384 | 93,322,696 | 75,197,896 | 75,197,896 | 184,345 -> 92,185 |
| 2 / 16384 | 93,322,696 | 93,322,696 | 93,322,696 | 184,345 -> 184,345 |
| 3 / 16384 | 44,408,264 | 30,197,704 | 27,074,504 | 61,465 -> 35,865 |
| 4 / 16384 | 93,323,080 | 75,204,180 | 75,204,180 | 184,345 -> 92,215 |

At the source test shape, linear plan reduces logical arithmetic by 32.48% while retaining 41,280 private coordinate/constant-group checks (the direct plan has 9,920). It does not reduce raw proof data. The warm native improvement is substantially smaller than the arithmetic reduction, consistent with the common nonlinear work, additional validations, copying, and first-fold recovery; this is not a measured hardware-counter attribution. At the distinct-address shape there is no mathematical saving; the correct production choice would be the existing strongest route without a pointless new plan. At the source layout the plan memory is about 395 KiB and must be charged against any reuse benefit. The study does not estimate a realistic cache hit rate, memory pressure, whole-chip fraction of runtime, or end-to-end Amdahl speedup.

## 4. Reproduction and next qualification

From the repository root:

```sh
cc -O3 -march=native -Wall -Wextra -Werror -Wno-misleading-indentation experiments/program-structure.c -o /tmp/program-structure
cc -O3 -march=native -DCOUNT -Wall -Wextra -Werror -Wno-misleading-indentation experiments/program-structure.c -o /tmp/program-structure-count
cc -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer -DCOUNT experiments/program-structure.c -o /tmp/program-structure-san
# Run each of these serially for seeds 123,456,789.
/tmp/program-structure 5 123 0 0  # warm
/tmp/program-structure 5 123 1 0  # cold
/tmp/program-structure-count 1 123 0 0
/tmp/program-structure-san 1 123 0 1
```

[Warm raw data, counts and sanitizer records](../results/program-structure-warm-x86_64.json), [cold raw data](../results/program-structure-cold-x86_64.json) include column headers, every sample in compact row arrays, source and executable SHA-256, and the same validation counts. Both measured source files are retained unchanged.

Next: collect actual compiled public Normalize/Compose/Wrap instruction and preprocessed-row distributions, using the existing public dummy-witness builder for a locating experiment first. Count active selector blocks, full address/padding signatures, exact basis dimensions and periods without serializing witness data. The actual pinned program may differ markedly from four_ops. Bind any plan to the immutable program and shape/proving-key identity, and qualify actual Rust/CPU kernel, resource ownership, stale-plan rejection, lookup preservation, exact transcript and independent whole-proof validation before claiming integration. This is an exact finite linear-algebra specialization of existing proof computations, not implementation of the complete 9/4 algorithm or tensor geometry compressor.
