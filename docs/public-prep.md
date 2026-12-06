# Public preprocessed tensor projection and deferred openings

## Scope and verified source

This independent study continues [persistent program bases and selective cubic coefficients](program-basis-suffix.md). It preserves the corrected complete 84 explicit ExtAlu assertions, all 61 skip coefficients, all five coefficients of every subsequent binary Zerocheck message, the subgroup claim, all 100 original openings, and closing evaluation. The two prior controls are unchanged MaterialLead and TreeLead. The inputs reconstruct the same public four_ops instruction/address/selector/multiplicity layout at real height 1000 (1024 padded), with independent synthetic operands and challenges. Other shapes/sizes are synthetic, not production distributions. No executor, lookup proof, actual Fiat--Shamir transcript, native upstream Rust prover, commitment, complete proof, or private workload was run. This is exact classical linear algebra and tensor contraction; not the complete matrix exponent 9/4 algorithm or the asymptotic tensor-geometry compressor. The protocol, statement, field, original columns, commitments, verifier, queries and security parameters are unchanged.

Pinned public Ziren source: [6dfbec033e36ebf8231a785fb509fd0f5451f609](https://github.com/ProjectZKM/Ziren/tree/6dfbec033e36ebf8231a785fb509fd0f5451f609), particularly [ExtAlu](https://github.com/ProjectZKM/Ziren/blob/6dfbec033e36ebf8231a785fb509fd0f5451f609/crates/recursion/core/src/chips/alu_ext.rs), [univariate skip](https://github.com/ProjectZKM/Ziren/blob/6dfbec033e36ebf8231a785fb509fd0f5451f609/crates/pcs/src/shard_level/univariate_skip.rs), [zerocheck suffix](https://github.com/ProjectZKM/Ziren/blob/6dfbec033e36ebf8231a785fb509fd0f5451f609/crates/pcs/src/shard_level/zerocheck_poly.rs), [program identity](https://github.com/ProjectZKM/Ziren/blob/6dfbec033e36ebf8231a785fb509fd0f5451f609/crates/recursion/core/src/runtime/program.rs) and [program cache](https://github.com/ProjectZKM/Ziren/blob/6dfbec033e36ebf8231a785fb509fd0f5451f609/crates/prover/src/program_cache.rs). Live main was refreshed at `d991994cb289fa335270f2b8f214132ddc1bc5f8`; all five files have identical blob identities at both revisions. Other source changes were not audited. The fixed preprocessed columns arise from the instruction stream, not from witness-dependent branching; the program and proving-key caches already exist. The plan here is derived data bound to the same immutable program/shape, not a new proving-key cache. No usable upstream Rust/dependency environment was available and no compiled Normalize/Compose/Wrap histogram was obtained. The test layout must not be treated as a production histogram.

## 1. Exact public column subspace (the primary improvement)

Let P be the full public preprocessed table with 40 columns, including zero padding. Let G be the 20 linear gate forms (four slots each with real, add, sub, mul and div-active-plus-div-soundness); these are linear in P. Form the expanded table [G|P] with the gate forms ordered first. Exact incremental row-space elimination over F=KoalaBear gives rank r <= 40 and a systematic section, selecting r actual coordinates U. Thus [G|P] = U T^T for the entire table, and every original column is a specified fixed F-linear combination of U. The rank g of G is the number of chosen gate coordinates, as the pivot order prioritizes them. Gate maps never require the passive coordinates. Each source row (including partial and virtual padding represented as zero) is independently checked against every reconstructed expanded coordinate; every computed public plan is attached to the original checked BlockPlan allocation and height. The inherited guard checks every preprocessed input word and every eliminated private coordinate before producing a reduced message; a stale or inconsistent source is rejected. The plan is constructed solely from the public columns, not the private witness, beta or later challenges.

Every interpolation and restriction is linear over the challenge extension E, so it commutes with T. Gate evaluations can be reconstructed from the selected coordinates at each message; original openings are reconstructed after the final binding challenge. The original beta linear term transposes through T: if beta_pub weights all 40 original public columns, the independent coordinates have weights T_pub^T beta_pub. This preserves every original assertion weight, every original opening and the linear GKR claim. The private main basis, split algebra, selective cubic leading coefficient, normalized claim and prefix handling are the exact prior implementations. The rank is minimal among fixed exact linear representations of the expanded table: any factorization through q coordinates gives rank <= q. This is not a lower bound on arbitrary algorithms, nor a statement about proof size or security. Row-space rank is determined from the actual public table, not inferred from opcode names.

For full four_ops rows every public address is affine in the row index, all flags and multiplicities are constant, and padding is zero. Thus the expanded table has only two independent columns (real indicator and one address coordinate); only one independent gate coordinate. This is a statement about the source layout. The other shapes are measured separately. The random high-entropy-address control deliberately has many independent public columns, so it tests the cost of trying to compress a table that does not have much rank structure.

## 2. Second tensor axis and exact high-first contraction

For each selected public column c, arrange its values into a matrix M_c[x,b] with high block index x and low skip-node index b=0..15. Exact row-space elimination gives rank d_c <= 16 and a systematic low-axis map D_c. Write M_c[x,b] = sum_k H_c[x,k] D_c[b,k], with H selected from original node values. Both factors and every reconstructed source coordinate are checked. Store the selected base-field H samples; the D maps are small. For low Lagrange vector l from the skip binding challenge, evaluate L_c[k]=sum_b l[b] D_c[b,k] once, then the public leaf c is sum_k H_c[x,k] L_c[k]. No private/challenge-specific data persist across proofs. The high-first public linear contribution to the skip is

```
b_pub[b] = sum_c beta'_c * sum_k D_c[b,k] * (sum_x eq_hi[x] H_c[x,k]).
```

This contracts the high axis first, then the fixed linear maps and beta. All original main-coordinate contributions are evaluated with the same inherited basis. Both schedules form the same quotient and 61 coefficients, using only challenges available before the skip; the skip binding challenge is not read before the message. The high-axis reduction uses canonical bounded uint64 products (four products below 2^64), with all reductions and scratch costs charged. A rowwise projected skip already avoids the 40 original public coordinates; high-first is an incremental comparison to that control, not a comparison to the unprojected original only.

After the skip the gates and folded B must still be available for every round. The first fold therefore computes B including the passive public coordinates even when these coordinates are not retained. Deferred paths retain just g gate-basis values plus B; the main basis is unchanged. After the last message and binding, let w[x] be the full suffix multilinear weight. For passive c, recover the exact original basis opening as

```
open_c = sum_k L_c[k] * (sum_x w[x] H_c[x,k]).
```

Then reconstruct all 40 original public openings from T. No commitments or openings are omitted. The code emits every round message before consuming that round's binding challenge; the final high weights cannot be used early. In a literal retained coordinate, the remaining work after the first fold is about nb-1 E folds, each including one E multiplication. Deferred evaluation needs d_c*nb base-by-extension products, bounded reductions, d_c E products and a shared high weight table; it already paid for first-fold evaluation to make B. For full low-axis rank 16 the extra base products can exceed a retained fold. A rank-two public table with one passive coordinate has very little remaining state to save, so full additional deferral is not presumed useful. The experiments directly compare all of these choices. These are scoped arithmetic explanations, not hardware-counter attribution.

## 3. Controls, measurements, and validation

Eight primary modes:

- MaterialLead and TreeLead: unchanged prior strong suffix paths including original 40 prep coordinates.
- Columns: exact global public column basis, rowwise projected GKR skip, direct 16-node leaf evaluation, retain all r coordinates.
- TwoAxis: same rowwise skip and retained basis, with exact low-axis leaf factorization.
- Deferred: TwoAxis, retain only g gate coordinates and B, exact final high-axis passive recovery.
- Joint: TwoAxis, high-first public part of GKR skip.
- JointDeferred: Joint with deferred passive coordinates; JointControl is identical code to Joint.

Primary warm and cold use the same reusable full two-axis plan for all new modes, even Columns. This is unnecessary setup for Columns and would be an unfair strongest cold comparison. The separately measured [focused patch](../experiments/public-prep-column-control.patch) builds only the global column map for Columns, no low-axis samples, validates that variant on every small fixture, and repeats six modes on all eight shapes at 1000 and 16384 real rows. It preserves the primary exact source and samples. The focused cold control is the appropriate column-only cold result. The primary rank map itself uses a fixed-capacity struct (including empty low-axis fields even in the focused column-only control). Further memory layout compaction is not claimed. Cold includes complete common hierarchy setup and appropriate new plan construction, use and destruction. Warm plans are built outside timing, with setup times separately recorded; all validation, challenge-dependent weights, skip, first fold, suffix, recovery, allocation and temporary destruction are charged. Output comparison is outside all timers. Field-only plans, fixtures and challenge inputs are outside. No native ARM or multithreaded timings, hardware counters or process RSS. State peak counts the two live main and public state buffers, not input/plan/scratch/allocator/total memory; additional public plans are recorded separately.

GCC 14.2.0, x86-64, one thread, `-O3 -march=native`. Three serial independent processes (seeds 123,456,789); warm three rotated samples, 1728 timed calls; cold two rotated samples, 1152; focused cold three rotated samples, 864. In all, 3744 native timings, 576 independent COUNT records, plus 64 primary and 48 focused ASan/UBSan small calls. Exploratory samples excluded. Every primary process runs 48 complete fixtures, 336 alternate paths, 3072 independent skip points, 400 independent binary points, full original openings and closing relation, 40 changed-last-binding-challenge comparisons (including independently recomputed messages/openings for that variant), 48 stale-public input rejections before result mutation, and 128 ring cases. Focused processes check 384 alternate paths. All timed outputs are compared to the same unchanged MaterialLead reference. Counts agree exactly across seeds for shapes 0--6; shape 7 deliberately randomizes opcodes, division flags, multiplicities and unique addresses per seed so counts can differ. Field primitives are shared with the independent oracle. This is not verification of a cryptographic proof.

Shapes 0--6 are the prior fixed slots, shared mixed, distinct mixed, periodic shared, partial/variable division gate, alternating aliases and alternating operations/bases. Shape 7 is a new negative control with randomly permuted unique address identifiers, random valid explicit ALU operations and multiplicities, and varied division flags; no cross-chip lookup is executed. Only 0/1000 is the public test layout. The other sizes and patterns are synthetic. All heights use the prior source row-padding rule.

## 4. Results

The table gives marginal medians in milliseconds, followed by medians of per-process ratios. `prior` denotes the faster of MaterialLead and TreeLead per process/shape; this avoids selecting the weaker prior comparison. The focused cold Columns ratio uses the new no-low-axis-plan control. Marginal times and paired ratio need not divide exactly. No confidence intervals; native A/A noise is material: primary warm JointControl/Joint per-process median range .89608..1.54015 across all shapes, .94185..1.02923 at 16384 rows; focused cold at 16384 .88528..1.14869. Do not interpret single-digit differences as robust speedups without further matched qualification.

| Shape / real rows | Rank r / gates g / sum d_c | Warm TreeLead ms | Warm Columns ms | Warm Joint ms | Warm JointDeferred ms | Columns/prior warm | Joint/prior warm | Joint/Columns warm | Columns/prior focused cold |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 / 1000 | 2/1/5 | 2.195 | 1.682 | 1.673 | 1.646 | 0.76078 | 0.75864 | 0.99416 | 0.85179 |
| 0 / 16384 | 2/1/3 | 37.956 | 29.085 | 28.878 | 28.319 | 0.76629 | 0.77147 | 0.96200 | 0.86026 |
| 1 / 16384 | 5/4/6 | 83.438 | 75.430 | 75.825 | 78.316 | 0.90802 | 0.90958 | 1.00524 | 0.99195 |
| 2 / 16384 | 5/4/6 | 101.111 | 95.938 | 95.331 | 93.791 | 0.95709 | 0.95104 | 0.99368 | 0.99738 |
| 3 / 16384 | 3/1/6 | 34.979 | 26.135 | 25.348 | 25.202 | 0.73832 | 0.72813 | 0.98620 | 0.83729 |
| 4 / 16384 | 15/10/67 | 89.009 | 82.789 | 83.257 | 80.637 | 0.94966 | 0.91506 | 0.96357 | 1.01346 |
| 5 / 16384 | 7/4/10 | 102.387 | 89.476 | 89.815 | 93.220 | 0.93973 | 0.93427 | 0.99975 | 1.00938 |
| 6 / 16384 | 8/4/12 | 52.226 | 44.984 | 43.733 | 43.965 | 0.86646 | 0.84237 | 0.97220 | 0.97716 |
| 7 / 16384 | 33/17/513 | 107.551 | 106.472 | 105.827 | 105.179 | 1.02429 | 1.01293 | 0.98890 | 1.08368 |

The source layout's warm Columns/prior per-seed ratios are .7849, .7572, .7608 (23.92% paired median time reduction), and focused cold .8039, .8956, .8518 (14.82% median reduction). The 16384 fixed-slot and periodic controls also show strong warm gains against the prior strongest baseline; focused cold retains meaningful gains for these two. Shared mixed and alternating structures have smaller warm improvements, mostly diminished by fresh setup. Shape 7's warm Columns/prior median 1.02429 and focused cold 1.08368 reject global enabling. At shape 7, full low-axis plan construction is particularly expensive and adds about 2.06 MiB at the largest size. The public rank distribution of actual compiled programs has not been measured.

The additional two-axis/high-first route yields real arithmetic reductions but no robust >=5% incremental native win over Columns across the measured shapes. Joint/Columns is compared directly in the table; JointDeferred/Joint is mostly near one (some regressions), and the strongest focused cold Columns often wins. At 16384 fixed slots JointDeferred can be faster than retained Joint, but its advantage does not generalize, and the passive rank is only one. Do not tune these more complicated routes globally. Prefer the simple checked column projection as the scoped candidate; admit even that only on measured public structure and actual prover proof validation. Deferred public recovery is an optional storage tradeoff, not a proven general performance win. No proof-wide extrapolation or multiplication of ratios from different studies.

### Logical arithmetic and storage

Counts use the established `mul + add + 2*wide - red` logical arithmetic convention; it is not an instruction, memory-access or timing measure. Public shape 7 counts are seed 123 only. Live state excludes the shared hierarchy (8,076,528 bytes at 16384 rows), public plan, input, equality arrays and scratch. The focused column-only plan adds 54,400 fixed-capacity bytes (including unused low-axis fields), while the two-axis plan adds the same plus the H payload. Counts shown for the warm path exclude plan construction, which is included in cold timing.

| Shape / real rows | TreeLead logical | Columns logical | Joint logical | JointDeferred logical | TreeLead -> Columns live bytes | Extra two-axis plan bytes |
|---|---:|---:|---:|---:|---:|---:|
| 0 / 1000 | 3,117,745 | 2,020,046 | 1,980,852 | 1,982,646 | 116,720 -> 43,760 | 55,680 |
| 0 / 16384 | 46,871,949 | 29,260,330 | 28,569,125 | 28,584,616 | 1,873,920 -> 706,560 | 66,688 |
| 1 / 16384 | 114,949,898 | 98,846,682 | 97,234,591 | 97,250,082 | 2,181,120 -> 1,105,920 | 78,976 |
| 2 / 16384 | 143,086,106 | 126,982,920 | 125,370,829 | 125,386,320 | 3,102,720 -> 2,027,520 | 78,976 |
| 3 / 16384 | 44,160,909 | 27,010,906 | 26,054,235 | 26,031,071 | 1,873,920 -> 737,280 | 78,976 |
| 4 / 16384 | 120,100,657 | 108,988,302 | 105,132,993 | 105,035,076 | 2,181,520 -> 1,413,520 | 328,832 |
| 5 / 16384 | 134,582,810 | 119,403,351 | 117,219,262 | 117,136,837 | 2,897,920 -> 1,884,160 | 95,360 |
| 6 / 16384 | 67,964,306 | 53,246,418 | 50,776,510 | 50,645,127 | 2,181,120 -> 1,198,080 | 103,552 |
| 7 / 16384 | 148,239,839 | 145,074,263 | 144,652,161 | 146,241,154 | 3,102,720 -> 2,887,680 | 2,155,648 |

At the source test height, simple projection reduces logical arithmetic 3,117,745 -> 2,020,046 (35.21%) and the two-live-buffer state payload 116,720 -> 43,760 bytes (62.51%). The plan adds 54,400 bytes for the focused column-only route; neither the state payload nor this arithmetic reduction is an RSS or proof-size claim. At 16384 fixed slots the state is 1,873,920 -> 706,560 bytes, independent of the low-axis plan; deferring the one passive coordinate reduces it only to 675,840. The rank-33 random-address control's full two-axis plan adds 2,155,648 bytes. All original output columns remain present at the required boundary.

## 5. Reproduction and next qualification

No new dependencies. The three previous experiment source files are unchanged. Generate the two include headers by renaming only the standalone mains. The focused patch applies to the new primary source; both measured source fingerprints and the patch fingerprint are recorded in the raw ledgers.

```sh
mkdir -p /tmp/public-prep
sed 's/^int main(/int program_structure_original_main(/' experiments/program-structure.c > /tmp/public-prep/program-structure-suffix-base.h
sed 's/^int main(/int basis_suffix_original_main(/' experiments/program-basis-suffix.c > /tmp/public-prep/program-basis-public-base.h
cc -O3 -march=native -Wall -Wextra -Werror -Wno-misleading-indentation -I /tmp/public-prep -I experiments experiments/public-prep.c -o /tmp/public-prep/run
cc -O3 -march=native -DCOUNT -Wall -Wextra -Werror -Wno-misleading-indentation -I /tmp/public-prep -I experiments experiments/public-prep.c -o /tmp/public-prep/count
cc -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer -DCOUNT -I /tmp/public-prep -I experiments experiments/public-prep.c -o /tmp/public-prep/san
patch -s -o /tmp/public-prep/public-prep-column-control.c experiments/public-prep.c < experiments/public-prep-column-control.patch
cc -O3 -march=native -Wall -Wextra -Werror -Wno-misleading-indentation -I /tmp/public-prep -I experiments /tmp/public-prep/public-prep-column-control.c -o /tmp/public-prep/focused
cc -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer -DCOUNT -I /tmp/public-prep -I experiments /tmp/public-prep/public-prep-column-control.c -o /tmp/public-prep/focused-san
# Serial processes for seeds 123,456,789.
/tmp/public-prep/run 3 123 0 0
/tmp/public-prep/run 2 123 1 0
/tmp/public-prep/count 1 123 0 0
/tmp/public-prep/focused 3 123 1 0
# Sanitizers: small fixtures and measured small calls.
/tmp/public-prep/san 1 123 0 1
/tmp/public-prep/focused-san 1 123 1 1
```

Raw series: [warm](../results/public-prep-warm-x86_64.json), [cold with full public plan](../results/public-prep-cold-x86_64.json), [focused stronger cold](../results/public-prep-focused-x86_64.json), [COUNT and sanitizers](../results/public-prep-count-x86_64.json). All samples, source and executable fingerprints, schema and validation counts retained. COUNT and sanitizer timings are not native performance evidence.

The next gate is an actual compiled public recursion program's ExtAlu (and other appropriate chips') public rank, low-axis rank and selector histogram, including real pinned shape and height. Use the existing public dummy-witness-shaped Normalize builder or actual public test programs and collect aggregate metadata only; do not infer the distribution from this reconstructed test. Qualify a simple public column map in a real proving implementation with the original commitments, all openings, unchanged transcript, lookup verification, independent verifier acceptance, real CPU phase/full-proof paired timing and resource ownership. The standalone source is not a Rust patch and no native upstream build or migration is claimed. Since the strongest simple path wins on low-rank shapes and complex second-axis/deferred variants lack robust incremental gains, do not expand synthetic shapes merely to show larger percentages. The objective is end-to-end proof generation time, not a forced use of a new mathematical theorem.
