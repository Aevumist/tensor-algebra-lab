# Consumer-specific projection for a Zerocheck skip and binary suffix

## Scope and source anchors

This is a standalone C experiment on synthetic valid rows for a **source-anchored constraint subcircuit**, not a complete Ziren AIR, a Rust/CUDA integration, a cryptographic transcript, or a full proof benchmark. The public source was read at [Ziren `6dfbec033e36ebf8231a785fb509fd0f5451f609`](https://github.com/ProjectZKM/Ziren/tree/6dfbec033e36ebf8231a785fb509fd0f5451f609). The relevant contracts are:

- [`univariate_skip.rs`](https://github.com/ProjectZKM/Ziren/blob/6dfbec033e36ebf8231a785fb509fd0f5451f609/crates/pcs/src/shard_level/univariate_skip.rs): 16-row Lagrange interpolation, 32 off-domain evaluations on two cosets, constraint quotient and GKR term, 61 message coefficients, 16-to-1 fold.
- [`zerocheck_poly.rs`](https://github.com/ProjectZKM/Ziren/blob/6dfbec033e36ebf8231a785fb509fd0f5451f609/crates/pcs/src/shard_level/zerocheck_poly.rs) and [`zerocheck_prover.rs`](https://github.com/ProjectZKM/Ziren/blob/6dfbec033e36ebf8231a785fb509fd0f5451f609/crates/pcs/src/shard_level/zerocheck_prover.rs): adjacent-pair (LSB) binary restrictions, prefix equality tables, padded-row correction, separate original-column openings.
- [`operations/add.rs`](https://github.com/ProjectZKM/Ziren/blob/6dfbec033e36ebf8231a785fb509fd0f5451f609/crates/core/machine/src/operations/add.rs): four gated carry Boolean constraints and gated Boolean selector constraint. Range lookups and enclosing chip/frame constraints are **not** part of this model.
- [`04_air.tex`](https://github.com/ProjectZKM/Ziren/blob/6dfbec033e36ebf8231a785fb509fd0f5451f609/docs/paper/sections/04_air.tex) and [`08_performance.tex`](https://github.com/ProjectZKM/Ziren/blob/6dfbec033e36ebf8231a785fb509fd0f5451f609/docs/paper/sections/08_performance.tex): protocol, degrees and public chip widths. The latter does not provide current per-chip height histograms or per-kernel CPU measurements. The synthetic heights below are not a claimed distribution from production.
- [`KoalaBear field parameters`](https://github.com/ProjectZKM/Plonky3/blob/5ccd557f5f1a21f5a4c4b0bad83da8729ba2f091/koala-bear/src/koala_bear.rs) at the revision in the pinned Ziren lockfile. The base field has p = 2130706433, generator 3, order-16 root 0x8dbd69c, and the challenge field is F[X]/(X^5+X^2-1).

The motivation is to find consumer-specific linear reductions and persistent finite tensor responses, not to claim a finite implementation of the 9/4 theorem or the asymptotic geometry network compressor. The constructions below are exact elementary algebra and conventional FFT factorizations. No protocol parameter, commitment, field, hash, or security assumption is changed.

## 1. Separate nonlinear features from original openings

Write a raw row as t=(a_0,...,a_3,b_0,...,b_3,v_0,...,v_3,g), with four byte limbs for each operand/result and one selector. Define c_-1=0 and

    c_i = (a_i+b_i-v_i+c_(i-1))/256.

The four carry constraints are g*c_i*(c_i-1). The gated selector constraint is g*g*(g-1). Their randomly weighted combination is a cubic in L(t)=(g,c_0,c_1,c_2,c_3), a rank-five linear projection of thirteen raw coordinates. The four carry coordinates are independent: the coefficient matrix on a_0,...,a_3 is triangular with diagonal 1/256. The gate adds an independent coordinate. The optional synthetic affine constraint a_0-17 adds an independent sixth feature and makes C(0) nonzero. Its weight, like the other constraint weights, is a generic quintic element in the experiment. Valid input rows have ordinary byte addition and a Boolean gate; in the affine fixture a_0 is fixed to 17. The feature identity itself is polynomial and is not conditioned on a valid row.

For every linear row transform U and fixed linear column map L, U(T L^T)=(U T)L^T. This includes interpolation on the 16-point domain, evaluation on each of the two cosets, and every binary restriction. A nonlinear consumer G can therefore receive only the projected columns while the independent linear GKR opening form B(t)=sum_j beta_j t_j and all thirteen final raw-column openings are retained. At the skip stage the number of transformed columns falls from 13 to 5 (or 6 in the affine fixture). This is not a 61.54% saving in complete runtime or trace area. It does not show that the remaining constraints of an enclosing chip have the same joint feature rank.

### Shared coset transform and complete first message

The strong FFT reference interpolates each raw column once via a 16-point inverse DFT and evaluates on the two required cosets with two twisted 16-point forward DFTs. The projected candidate does the same on its five or six feature columns, including construction of every feature. A separate dense control uses four-product bounded u64 accumulation: 4*(p-1)^2 < 2^64. A projected dense control separates the effect of feature reduction from the FFT. No candidate reduces the 32 coset outputs or the original thirteen openings.

The constraint response on the valid 16-point domain, including padding correction, vanishes. Its degree is at most 45, so the quotient by Z^16-1 has degree at most 29. All variants reconstruct this quotient identically. On coset h*D, divide constraint values by h^16-1, perform an inverse DFT and remove the h^k twist. This gives residues R_h[k]=q_k+h^16 q_(k+16). For h=3 and 9, solve the two-by-two linear system for q_k and q_(k+16); the two unused highest coefficients are checked zero. The GKR linear contribution and low-bit equality polynomial are interpolated separately; their sum/product gives all 61 coefficients. A common explicit Lagrange evaluation produces the 16-to-1 fold at the fixed challenge. The independent oracle checks the degree-at-most-60 message at 64 distinct base points, not just at the original coset points, and checks its domain sum against the original-row weighted opening claim. The quotient construction assumes valid rows, as does the production prover's skip algorithm. It is not a new rejection or validity test for adversarial traces.

## 2. LSB folds and the singleton response

The preceding LogUp experiment caches a short chip through many MSB restrictions while its materialized support is unchanged. Zerocheck here binds adjacent LSB pairs, so the number of real rows instead shrinks by ceil(h/2) at each binary step. Applying the earlier cache unchanged to a multi-row chip is invalid. A real singleton with a remaining virtual zero tail has the needed structure.

Let t be the remaining raw row, rho its current boundary-padding value, C_0=C(0), and B the linear opening form. At restriction X the row is (1-X)t and the boundary pad is rho+(1-rho)X. If C(st)=C_0+s C_1(t)+s^2 C_2(t)+s^3 C_3(t), its corrected response is

    C((1-X)t)+B((1-X)t)-C_0*(rho+(1-rho)X)
      = (1-X)*R_1 + (1-X)^2*R_2 + (1-X)^3*R_3,
    R_1 = C_1(t)+B(t)+C_0*(1-rho),
    R_2 = C_2(t), R_3 = C_3(t).

Multiply by the remaining equality weight and the active linear equality factor to produce the same degree-four message. After challenge r, each R_j is multiplied by (1-r)^j. The original row need only be scaled once at the end by the product of (1-r). No division by an already-bound equality prefix is needed, even when the prefix is zero. In the implemented candidate the cache begins with at least two binary variables left. Otherwise use the normal path. This is a particular low-dimensional persistent response, not a claim about arbitrary high-degree circuits or multiple simultaneously nonzero rows.

## 3. Strong controls and alternative complete schedules

Every mode runs the same entire synthetic skip-plus-binary statement, including all raw openings and closing value. Timing includes temporary allocation and destruction, every transform, feature construction, coefficient reconstruction, equality weights, folds, padding, original openings and per-round checks; common field-only plan setup and deterministic input creation are outside the timer. These are warm-plan single-thread comparisons. The byte-equivalence comparison to the FFT reference is outside the timer. All modes use the same canonical modular arithmetic; extension multiplication uses bounded raw groups for the convolution and the exact quintic reduction. In binary rounds the raw reference shares local linear feature computation across all evaluated points (apply L to the low row and slope once), rather than artificially repeating it. It folds the raw rows and uses a separate B response. Large rounds use a normalized claim to recover one endpoint from the nonzero active anchor; rounds with at most eight pairs evaluate all four cubic nodes instead of paying for an inversion. There is no division by an equality prefix. The zero-anchor case selects the other endpoint.

| Mode | Name | Full schedule |
|---|---|---|
| 0 | Dense | Wide direct interpolation of raw columns, strong raw suffix |
| 1 | FFT | Shared inverse/twisted forward transforms of raw columns, strong raw suffix |
| 2 | ProjectSkip | Project then FFT in skip; strong raw suffix (main control for later changes) |
| 3 | Project | Keep only projected columns and B in suffix; deferred raw openings via direct weight products |
| 4 | Cache | Mode 3 plus singleton homogeneous response |
| 5 | HighFirst | Mode 3 with high-bit weights contracted into raw base rows first, then 16 Lagrange weights |
| 6 | HighCache | Mode 5 plus singleton response |
| 7 | SkipCache | Mode 2 plus singleton response; retain the original final row and scale it once |
| 8 | Control | Exactly mode 2, re-run as same-source A/A |
| 9 | ProjectDense | Mode 2 with wide direct interpolation instead of FFT |

Modes 3-6 charge all the original-opening reconstruction work. They cannot make it disappear merely by dropping raw columns from the nonlinear consumer. In particular, the high-first rearrangement eliminates a per-row full extension multiplication in the deferred raw opening, but does not eliminate its second pass through the original trace. It is not admitted on the tested dense or moderately ragged shapes.

## 4. Measured evidence and decisions

Final normal runs: three separate processes, five samples per mode and shape, process seeds 1,2,3, rotated order. Total 900 timed complete synthetic calls, plus 18 independent FFT reference computations. Separate count builds: three processes, one call per mode/shape each (180 count calls; counts invariant across seeds for these shapes). Sanitizer build: 60 complete timed-path calls, with ASan and UBSan enabled; no sanitizer timing is used in the native comparisons. Each invocation first checks 384 transform cases (all real-prefix lengths 1..16, basis and random inputs) and 96 small complete statements with independent dense evaluation. The 96 cases span 12 heights, two constraint forms and four fixed challenge patterns, including partial blocks, on-domain first challenge, zero/one binary challenges and a zero equality prefix. Every mode's complete message and output record equals the independent reference. This is differential arithmetic evidence, not an end-to-end transcript security test.

The reported logical-work count is fm+fa+5(sm+ea)+49em+2*wide_products-wide_reductions. `fm,fa` are canonical base multiplies and adds/subtracts; `sm,ea` are base scalings and extension adds/subtracts; `em` is a 25-product quintic convolution plus 16 convolution additions and 8 reduction additions; the last term charges the raw dense products and their internal additions, while group additions are counted in fa. The wide group reductions are recorded separately. The ledger includes the measured-path arithmetic checks; it is neither a CPU instruction count nor a model of modular-reduction latency. No claim about memory traffic or peak RSS is made.

| Real rows | Logical cube dimension | Affine fixture | FFT (mode 1) logical work | ProjectSkip (mode 2) logical work | Mode 2/1 paired time ratio, median [min,max] | SkipCache / ProjectSkip, median [min,max] |
|---:|---:|---:|---:|---:|---|---|
|32|18|0|184529|179617|0.94131 [0.82040,0.94196]|0.70756 [0.70748,0.71089]|
|32|18|1|188962|184600|0.95548 [0.95039,1.10084]|0.69542 [0.60499,0.70081]|
|4093|14|0|4763075|4134291|0.80460 [0.78882,0.82613]|0.99839 [0.91720,1.05940]|
|4093|14|1|4904994|4346610|0.82563 [0.78643,0.82617]|0.99092 [0.98943,1.06088]|
|32768|15|0|36964133|31934245|0.79998 [0.71720,0.80904]|1.00244 [0.99700,1.01349]|
|32768|15|1|38089328|33622640|0.83162 [0.83086,0.83344]|0.99645 [0.98207,1.06559]|

For the large carry-only shape, the mode 2 logical saving is 13.61%; the ratio 0.79998 is a 20.00% single-thread time reduction against the already FFT-based control. Against the projected dense path (mode 9), the FFT gain is only 6.24% in that shape, so ordinary FFT improvement and projection improvement must not be conflated. The 32-row singleton cache spans 13 binary rounds. In the carry-only fixture it reduces 179617 to 122197 logical operations (31.97%) and improves paired time by 29.24% relative to ProjectSkip. In the affine fixture it reduces 184600 to 123776 (32.95%) and improves paired time by 30.46%. The 4093-row shape has only two singleton rounds and no reliable incremental runtime advantage. The dense 32768-row shape has none and modes 2 and 7 execute the same arithmetic. The overall mode 8/2 A/A range is 0.86422..1.03366; noise and mode-specific overheads matter for small differences. Ranges are process medians, not confidence intervals.

Retain mode 2 as a promising source-anchored subcircuit experiment and the mode 7 singleton response for long virtual tails. Do not promote the full persistent projected suffix or its high-first raw reconstruction on these results: at 32768 rows, mode 3/2 is 1.05002 or 1.07030, and mode 5/2 is 1.02378 or 1.03384. The negative outcome is a full-cost consequence of needing all original openings, not a contradiction of the projection identity. The strongest variant depends on actual AIR rank, active support, extension arithmetic and the actual proof pipeline.

## 5. Reproduction and next decision

```
cc -O3 -march=native -std=c11 -Wall -Wextra -Werror experiments/zerocheck-consumer.c -o /tmp/zc-run
cc -O3 -march=native -std=c11 -Wall -Wextra -Werror -DCOUNT experiments/zerocheck-consumer.c -o /tmp/zc-count
cc -O1 -g -std=c11 -Wall -Wextra -Werror -fsanitize=address,undefined -fno-omit-frame-pointer experiments/zerocheck-consumer.c -o /tmp/zc-sanitize
for seed in 1 2 3; do /tmp/zc-run 5 "$seed"; done
for seed in 1 2 3; do /tmp/zc-count 1 "$seed"; done
ASAN_OPTIONS=detect_leaks=1 /tmp/zc-sanitize 1 31
```

See `results/zerocheck-consumer-x86_64.json` for every final row and the exact source/binary hashes. Timing is standalone Linux x86-64 C, not Apple Silicon, not real Ziren kernel timing. No dependencies or other repositories are modified. A real deployment would require identifying the joint linear-feature spaces of *all* nonlinear constraints in an AIR or carefully partitioned constraint groups, charging projection and all opening/lookup obligations, using actual chip shapes and optimized packed field kernels, and checking unchanged full Fiat-Shamir transcript, verification and complete proof costs. For a cubic polynomial over this characteristic, the simultaneous kernel of the directional derivative coefficient vectors gives its translation-invariant directions and hence an exact certificate for a linear feature projection. Compute the corresponding intersection across independently required constraints (not just a random batching accident). This is a promising next generalization, not an implemented symbolic AIR optimizer. No paper-driven end-to-end acceleration has been established.
