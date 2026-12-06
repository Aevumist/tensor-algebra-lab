# Tensor Algebra Lab

An independent research project exploring exact finite-field matrix multiplication, tensor complexity, and practical acceleration of zero-knowledge proof generation.

The goal is reproducible end-to-end prover acceleration at fixed proof semantics and security parameters, not merely a smaller asymptotic exponent. The research uses public papers and synthetic data only. No performance claims without measurements against strong baselines.

## Research directions

- Constructive matrix multiplication from polynomial packings and shared-leg degenerations.
- Exactification, finite-field feasibility, and full costs of encoding, bilinear products, decoding, memory, and precomputation.
- Euclidean geometry in the asymptotic spectrum of tensors as a source of theoretical constraints and hypotheses, not a ready-made fast algorithm.

## References

- OpenAI, [An Upper Bound of 9/4 for the Matrix Multiplication Exponent](https://github.com/openai/math/tree/main/preprints/Matrix-Multiplication-Nine-Fourths-October-2-2026), 2026-10-02.
- Rafael Pass, [Matrix Multiplication from Polynomial Packings](https://arxiv.org/abs/2610.28627), 2026-10, revised v2.
- Alimzhan Amanov, Maxim van den Berg, Jeroen Zuiddam, [Multiplying matrices via polynomials: exposition and barriers](https://arxiv.org/abs/2610.30054), 2026-10.
- Amir Shpilka, [Exposition of OpenAI's Matrix Multiplication in Exponent 9/4 (and an explicit algorithm)](https://eccc.weizmann.ac.il/report/2026/281/), 2026-10-27.
- OpenAI, [The matrix multiplication exponent is nine fourths](https://github.com/openai/math/tree/main/preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026), 2026-11-24.
- OpenAI, [Euclidean geometry in the asymptotic spectrum of tensors](https://github.com/openai/math/tree/main/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026), 2026-11-24.

These are research manuscripts; asymptotic arithmetic bounds and their formalization scopes must be distinguished from finite-size implementation results.

## Native CPU experiments

See [the benchmark protocol](docs/native-benchmark.md) for exact correctness checks, a strong lazy-reduction baseline, and the fresh/reused-plan comparison. Native performance remains unmeasured until the local run.

[Coordinate-factorized and streaming contraction](docs/coordinate-contraction.md) adds plan-free exact evaluation and a factored-layout control. Native performance of these candidates is pending.

[Balanced primal/dual projection and fused fold](docs/balanced-consumer.md) records exact finite constructions and their charged costs. The separate [Montgomery-domain FRI fold benchmark](docs/native-fri-fold.md) compares fused and strong direct scalar kernels in the same representation and data layout. Native FRI validation and timing are pending.

[Joint interpolation and compact LDE](docs/joint-lde-consumer.md) derives and checks a shared-label producer/consumer fusion, retaining both coefficient and evaluation outputs. The public workload projection charges array movement separately from arithmetic; native timing is pending.

[Native joint LDE benchmark](docs/native-joint-lde.md) adds matched Montgomery-domain radix and fusion controls for both retained-coefficient and coefficient-only contracts. Native validation and timing are pending.

[Finite crossing and complementary subspaces](docs/finite-crossing.md) executes the integral two-cut identity, derives explicit finite rank factors, and certifies a restricted six-party width-profile obstruction. No native or proof acceleration follows yet.

[Exact shells and closed crossing contractions](docs/closed-crossing.md) executes a shell-specific crossing, certifies a two-center routing obstruction, and obtains strict finite logical arithmetic savings on suitable complete synthetic trace contractions. Actual CPU and proving-time gains remain unmeasured.

[Persistent star responses and transposed crossing](docs/persistent-star-sumcheck.md) executes complete graph-structured sumcheck messages with exact mixed extension challenges, against equally persistent direct contraction controls. Native timing and a matching production proof workload remain open.

[Equality-weighted persistent star sumcheck](docs/weighted-star-sumcheck.md) handles full cubic messages, zero-prefix cases, separable edge weights and field-aware direct controls. Actual deployed-workload applicability and native performance remain open.

[Independent SHA-256/Merkle instruction scheduling](docs/sha256-merkle.md) preserves every compression and tree node, with measured native x86-64 timing and explicit limits.

[WHIR STIR sparse partial Fourier transform](docs/whir-stir-sparse.md) derives and executes the exact joint subgroup weight map on Ziren 2.1 core schedule shapes, including a stronger typed direct control and a negative later-round timing result. This is classical FFT pruning, not a new exponent or proof-level acceleration.

[Persistent low-rank LogUp-GKR responses](docs/logup-persistent-response.md) derives and executes a complete layer arithmetic schedule with an invertible rank-two shear and cached centered responses for consecutive identity-padded folds, including same-source and scale-only controls, original openings and adjacent layer claims. Strict savings and native timing are shape-dependent; this is not a Ziren runtime or end-to-end proof result.

[Consumer-specific Zerocheck projection](docs/zerocheck-consumer.md) tests a source-anchored gated carry subcircuit through a complete univariate skip and binary suffix with all original openings. Early linear projection and singleton homogeneous-response caching win on suitable synthetic shapes, while persistent projected suffixes with deferred original openings do not beat the stronger control. No whole-chip or proof-level acceleration is claimed.

[Exact AIR feature certificates, degree-aware quotient construction, and persistent split-algebra coordinates](docs/air-degree.md) analyzes five complete explicit source-anchored recursion-chip assertion sets, executes every skip and binary message and original opening on synthetic inputs, and compares high-coefficient Select contraction and ExtAlu Frobenius diagonalization against stronger nonlinear-split and grouped Karatsuba controls. Benefits are shape-dependent; the larger diagonal path does not establish a native advantage over the strongest control. No Rust integration or complete cryptographic proof measurement is claimed.

[Public selector degree and joint weighted ExtAlu skip contraction](docs/joint-skip.md) changes the skip computation graph using preprocessed program selectors and a block-axis contraction, with exact first-fold validation and shape-dependent native gains against wide degree and selector-aware controls. It corrects the earlier ExtAlu multiplication sign transcription and proves a restricted generic single-ring-product obstruction. No whole-prover speedup or full paper algorithm is claimed.

[Public program incidence and linear-basis specialization](docs/program-structure.md) reconstructs the public ExtAlu `four_ops` instruction layout and tests checked address reuse, program-specific linear elimination and periodic input evaluation through the same skip and first-fold outputs. Warm and cold native series compare against precomputed-selector and joint-contraction controls; gains are shape-dependent and no compiled recursion-program histogram or complete proof is claimed.

[Persistent program bases and selective cubic coefficients](docs/program-basis-suffix.md) extends the checked public ExtAlu skip through every binary message and all original openings using exact child-space joins. Strong materialized controls show no robust incremental time gain from persistent storage, while direct selective cubic leading coefficients reduce the measured full Zerocheck arithmetic on several synthetic shapes. No actual verifier acceptance or proof-wide speedup is claimed.

[Public preprocessed tensor projection and deferred openings](docs/public-prep.md) factors the fixed preprocessed columns and low skip axis exactly, transposes the public GKR term and tests retained versus deferred opening coordinates through every Zerocheck message. Warm and fully charged cold studies (including a focused column-only setup control) favor simple column projection on low-rank layouts; the additional two-axis contraction and deferral have no robust incremental native win. A high-entropy public control rejects global enabling. No actual prover integration or proof-wide speedup is claimed.

[Compiled public Ziren program structure probe (trial)](experiments/ziren-program-profile/README.md) provides a pinned, isolated local runner for actual upstream recursion program builders and native ALU preprocessed traces. The standalone C analyzer and Python aggregate checks have passed independent finite-field and malformed-input tests; the Rust export entry remains uncompiled and requires host qualification. No compiled-program histogram or proof performance result is claimed.
